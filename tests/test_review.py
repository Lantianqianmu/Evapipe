import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from final_review import annotate_genomic_linkage, review
from four_field import intron_gate, substitutions
from marker_fit import single_signal_exon


class ReviewTest(unittest.TestCase):
    def test_exon_signal_is_pooled_across_drb(self):
        panel = {"DRB1": (["2.12", "3.12"], [("DRB1*01:01", (1, 2))]),
                 "DRB4": (["2.12", "3.12"], [("DRB4*01:01", (3, 4))])}
        self.assertEqual(single_signal_exon(panel, Counter({1: 10, 4: 4})), 2)
        self.assertIsNone(single_signal_exon(panel, Counter({1: 10, 4: 5})))

    def test_intron_gate_is_locus_specific(self):
        m = {"indexed_intron_markers.A": 10, "covered_intron_markers.A": 1,
             "intron_fragments.A": 10000}
        self.assertEqual(intron_gate("A", m, None), "NO_GENOMIC_REFERENCE")
        self.assertEqual(intron_gate("A", m, True), "LOW_INTRON_SUPPORT")
        m["covered_intron_markers.A"] = 2
        self.assertIsNone(intron_gate("A", m, True))
        self.assertEqual(intron_gate("B", m, True), "NO_INTRON_CONTROLS")

    def test_cluster_is_one_contrast(self):
        seqs = ["ACGTACGTAG" + variant + "TGTCCAGTCG" for variant in ("CACAG", "CATCG")]
        self.assertFalse(list(substitutions(seqs, [3])))
        self.assertEqual(list(substitutions(seqs, [3], 5)), [({seqs[0]: 1, seqs[1]: 2}, True)])

    def test_single_exon_locus_competes_before_final_review(self):
        with tempfile.TemporaryDirectory() as name:
            d = Path(name)
            (d / "markers.tsv").write_text("".join(
                f"{'A'*24}{base} A {i} 1\n" for i, base in enumerate("ACGT", 1)))
            a, b, c = "A*01:01", "A*02:01", "DRB3*01:01"
            panel = {"A": (["1.12", "2.12"], [(a,(1,2)),(b,(1,3))]),
                     "DRB3": (["2.12","2.47"], [(c,(1,3))])}
            lane = d / "counts"
            lane.write_text("%1,2\t60\n%1,3\t30\n")
            original = {"A":[a,b], "DRB3":[]}
            metrics = Counter({"assigned.A":90, "assigned.DRB3":30})
            before = review(d, panel, original, {}, {}, [lane], d, metrics)
            self.assertEqual(before[1]["A"], [a,b])
            single = {"DRB3": dict(groups=[[c]],support=[30],total=30,
                                   explained=30,single_count=30)}
            after = review(d, panel, original, {}, single, [lane], d, metrics)
            self.assertEqual(after[1], {"A":[a], "DRB3":[c]})
            self.assertIn("LOW_SECOND_FRAGMENT_SUPPORT", after[0]["A"][2])
            self.assertNotIn("A", after[2])

    def test_genomic_split_flags_excess_but_preserves_both_alleles(self):
        background = [
            dict(gene="DRB1", allele_1="DRB1*13:01", allele_2="DRB1*15:01"),
            dict(gene="DRB3", allele_1="DRB3*03:01:01", allele_2=""),
            dict(gene="DRB5", allele_1="DRB5*01:01", allele_2=""),
        ]
        a, b = "DRB3*03:01:01:01", "DRB3*03:01:01:02"
        row = dict(gene="DRB3", allele_1=a, allele_2=b, status="FOUR_FIELD_RESOLVED")
        for _ in range(2):
            annotate_genomic_linkage([row], background)
        self.assertEqual((row["allele_1"], row["allele_2"]), (a, b))
        self.assertEqual(row["status"].split(";"), [
            "FOUR_FIELD_RESOLVED", "UNEXPECTED_LINKAGE_COPY_COUNT_DRB3",
            "EXCESS_ACCESSORY_ALLELE_COUNT"])

    def test_full_marker_combinations_across_exons_and_competitors(self):
        from final_review import marker_combinations
        from fragment_fit import FragmentComparisons

        with tempfile.TemporaryDirectory() as name:
            d = Path(name)
            (d / "markers.tsv").write_text("".join(
                f"{'A'*23}{suffix} A {i} 1\n"
                for i, suffix in enumerate(("AA","AC","AG","AT","CA"), 1)))
            a, b, c = "A*01:01", "A*02:01", "C*01:01"
            panel = {"A": (["1.12", "2.12", "3.12"], [(a, (1,2,3)), (b, (1,2,4))]),
                     "C": (["1.12", "2.12"], [(c, (1,5))])}
            lane = d / "counts"
            # ID 20 is a genomic flank. A fragment with both 3 and 4 is discordant.
            # The last signature ties C and is excluded from A evidence.
            lane.write_text("%1,3,20\t7\n%2,4\t6\n%1,2\t11\n%1,3,4\t3\n%1,3,5\t99\n")
            votes = marker_combinations(FragmentComparisons(d, panel, []),
                                        {"A": [a,b], "C": [c]}, [lane], d)
            self.assertEqual(votes["A"], (7,6,11,3))

    def test_non_drb_genomic_phasing_excludes_homologs_and_partner(self):
        from fragment_fit import FragmentComparisons, genomic_votes

        with tempfile.TemporaryDirectory() as name:
            d = Path(name)
            (d / "markers.tsv").write_text("".join(
                f"{'A'*24}{base} B {i} 2\n" for i, base in enumerate("ACGT", 1)))
            (d / "manifest.json").write_text('{"genomic":{"panel_flanks":true}}')
            a, b, p = "B*01:01", "B*02:01", "B*03:01"
            model = FragmentComparisons(d, {"B": (["1.12", "2.12"],
                                         [(a,(1,2)), (b,(1,3)), (p,(1,4))])}, [])
            model.add(a, b, p)
            (d / "genomic.tsv").write_text(
                f"{a} 10 11 12\n{b} 10 11 12\n{p} 11\nC*01:01 12\n")
            lane = d / "counts"
            lane.write_text("%2,10\t13\n%3,11\t23\n%3,12\t19\n")
            key = a,b,p
            votes = genomic_votes(model, {key:(0,0,55)}, [lane], d)
            self.assertEqual(votes[key], (13,0,42))
