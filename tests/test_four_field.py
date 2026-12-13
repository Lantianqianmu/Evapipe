import csv
import hashlib
import json
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from four_field import infer


def table(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class GenomicPairs(unittest.TestCase):
    def test_joint_phase_and_missing_observations(self):
        # Two coding groups, each with both SNP states. Without phase,
        # A1/B2 and A2/B1 explain the same set of observations.
        names = ["A*01:01:01:01", "A*01:01:01:02", "A*02:01:01:01", "A*02:01:01:02"]
        def fit(classes):
            return infer(names, [3, 12], classes)[0]
        self.assertEqual(fit({(5, 10): 40, (10, 5): 30}),
                         ["A*01:01:01", "A*02:01:01"])
        for i, j in [(1, 8), (2, 4)]:
            self.assertEqual(fit({(i, 15-i): 25, (j, 15-j): 24}),
                             [names[i.bit_length()-1], names[j.bit_length()-1]])
        # The other parent has no sequence at this site.
        self.assertEqual(fit({(1, 2): 30}), ["A*01:01:01", "A*02:01:01"])

    def test_small_minor_component_does_not_split_a_coding_call(self):
        names = ["C*01:01:01:01", "C*01:01:01:02"]
        self.assertEqual(infer(names, [3], {(1, 2): 200, (2, 1): 3})[0], names[:1])
        self.assertEqual(infer(names, [3], {(1, 2): 3})[0], ["C*01:01:01"])
        self.assertEqual(infer(names, [3], {(1, 2): 20, (2, 1): 19})[0], names)

    def test_four_field_cli_and_default(self):
        rng = random.Random(119)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        cds, flank = dna(300), dna(95)
        names = ["A*01:01:01:01", "A*01:01:01:02"]
        sequences = [cds[:170] + flank[:42] + base + flank[43:] + cds[170:] for base in "AG"]
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            nuc, genomic = d / "nuc.fa", d / "gen.fa"
            idx, dest = d / "idx", d / "out"
            nuc.write_text("".join(f">{n}\n{cds}\n" for n in names))
            genomic.write_text("".join(f">{n}\n{s}\n" for n,s in zip(names, sequences)))
            fq1, fq2 = d / "R1", d / "R2"
            def run(*args, ok=True):
                return subprocess.run([sys.executable, ROOT / "evapipe", *args],
                                      capture_output=True, text=True, check=ok)
            def inputs(signals):
                with fq1.open("w") as r1, fq2.open("w") as r2:
                    for i, (seq, quality) in enumerate(signals):
                        r1.write(f"@{i}/1\n{cds[:120]}\n+\n{'I'*120}\n")
                        r2.write(f"@{i}/2\n{seq}\n+\n{quality*len(seq)}\n")
            cmd = ("genotype", "--fq", fq1, fq2, "-i", idx, "-o", dest,
                   "-g", "A", "--calls-only", "-s", "unit")
            path = dest / "unit_evapipe_calls.tsv"
            audit = dest / "unit_four_field.tsv"
            run("index", nuc, "-o", idx)
            inputs([(sequences[0][165:265], "I")] * 20)
            self.assertIn("NO_GENOMIC_REFERENCE", run(*cmd, "--fields", "4").stderr)
            self.assertEqual(table(path)[0]["allele_1"], "A*01:01:01")
            run("index", nuc, "--genomic", genomic, "-o", idx)
            self.assertIn("NO_INTRON_CONTROLS", run(*cmd, "--fields", "4").stderr)
            annotation = d / "introns.tsv"
            digest = hashlib.sha256(sequences[0].encode()).hexdigest()
            annotation.write_text("allele\tsha256\tintrons_1based_inclusive\n"
                                  f"{names[0]}\t{digest}\t171-265\n")
            run("index", nuc, "--genomic", genomic, "--introns", annotation, "-o", idx)
            genomic.unlink()
            for which in (0, 1):
                inputs([(sequences[which][165:265], "I")] * 20)
                run(*cmd, "--fields", "4")
                self.assertEqual(table(path)[0]["allele_1"], names[which])
                self.assertEqual(table(audit)[0]["informative_fragments"], "20")
            inputs([(s[165:265], "I") for s in sequences] * 15)
            run(*cmd, "--fields", "4")
            row = table(path)[0]
            self.assertEqual([row["allele_1"], row["allele_2"]], names)
            self.assertEqual(row["coding_allele_1"], "A*01:01:01")
            self.assertFalse(row["coding_allele_2"])
            for read, quality in [(cds[80:180], "I"), (sequences[0][165:265], "!")]:
                inputs([(read, quality)] * 30)
                run(*cmd, "--fields", "4")
                self.assertEqual(table(path)[0]["allele_1"], "A*01:01:01")
                self.assertEqual(table(audit)[0]["result"], "LOW_INTRON_SUPPORT")
            run(*cmd)
            self.assertFalse(audit.exists())
            self.assertNotIn("coding_allele_1", table(path)[0])
            self.assertEqual(json.loads((dest/"unit_metrics.json").read_text())["fields"], 3)
            original = path.read_bytes()
            run(*cmd, "--fields", "3")
            self.assertEqual(path.read_bytes(), original)
            (idx / "four-field.reference").write_bytes(b"changed")
            self.assertIn("checksum", run(*cmd, "--fields", "4", ok=False).stderr)
            self.assertEqual(path.read_bytes(), original)

    def test_shared_variant_requires_independent_locus_anchor(self):
        from four_field import screen, fragment_classes
        from types import SimpleNamespace
        rng = random.Random(532)
        common = "".join(rng.choices("ACGT", k=220))
        seqs = [common[:145] + base + common[146:] for base in "GT"]
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            # The diagnostic T word is present on a different gene. Both
            # directions of the contrast must use an independent locus anchor.
            (d / "genomes.fa").write_text(
                f">A\n{seqs[0]}\n>A\n{seqs[1]}\n>B\n{seqs[1][110:]}\n")
            scanner = ROOT / "bin/evapipe-kmers"
            probes, limit = screen({"A": (["a", "b"], [3], seqs)}, d, scanner)
            args = SimpleNamespace(fq1=[d / "first"], fq2=[d / "second"], threads=1)
            with args.fq1[0].open("w") as r1, args.fq2[0].open("w") as r2:
                for i in range(25):
                    variant = seqs[i % 2][120:180]
                    mate = common[:85] if i < 13 else "N" * 85
                    r1.write(f"@{i}/1\n{variant}\n+\n{'I'*60}\n")
                    r2.write(f"@{i}/2\n{mate}\n+\n{'I'*85}\n")
            counts = fragment_classes(probes, limit, args, d, scanner)
            self.assertEqual(counts["A"], {(1, 2): 7, (2, 1): 6})

    def test_one_resolved_group_does_not_force_the_other(self):
        names = ["C*01:01:01:01", "C*01:01:01:02", "C*02:01:01:01", "C*02:01:01:02"]
        # The last two candidates have identical observations.
        pair, retained, tested, _, survivors = infer(names, [3, 12], {(1, 14): 10, (12, 3): 30})
        self.assertEqual(pair, ["C*01:01:01:01", "C*02:01:01"])
        self.assertEqual((retained, tested), (2, 4))
        self.assertEqual(survivors.split(","), [names[0], names[2], names[3]])
