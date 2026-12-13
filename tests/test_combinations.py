import itertools
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from combination_fit import rerank
from four_field import dosage, infer


class Resolution(unittest.TestCase):
    def test_joint_coding_replacements_in_two_exons(self):
        with tempfile.TemporaryDirectory() as temp:
            d = Path(temp)
            markers = list(itertools.product("ACGT", repeat=2))
            (d/"markers.tsv").write_text("".join(
                "A"*23+"".join(w)+f" A {i} 1\n" for i,w in enumerate(markers[:8],1)))
            a,b,c,e = ["A*01:01:0"+i for i in "1234"]
            panel = {"A": (["1.12", "1.40", "2.22"],
                           [(a,(1,2,3)),(b,(4,5,6)),(c,(1,2,7)),(e,(4,5,8))])}
            lane = d/"counts"
            lane.write_text("%1,2,7\t90\n%4,5,8\t85\n%1,2,3\t1\n%4,5,6\t2\n")
            updates = {"A": ([a,b],None,[])}
            results = {"A":{"evaluate": lambda pair: (0, [[a,c],[b,e]])}}
            metrics = {}
            rerank(d,panel,results,{"A":[a,b]},{"A":{"double":[a,b]}},
                   updates,{},[lane],d,metrics)
            self.assertEqual(updates["A"][0],[c,e])
            self.assertEqual(metrics["coding_pair_tests"], {"A":4})
            self.assertIn("COMBINATION_REVISED",updates["A"][2])

    def test_reopen_lower_scoring_genotype_when_minor_signature_is_noise(self):
        names = ["A*01:01:01:01", "A*01:01:01:02", "A*02:01:01:01"]
        # A low-level state can increase the union score despite severe imbalance.
        counts = {(5,2):1800, (2,5):10}
        self.assertEqual(infer(names, [3,4], counts)[0][0],names[1])
        masks, n = dosage(names, [(0,81,[(5,1800),(2,10)])])
        self.assertEqual(n,1)
        self.assertEqual(infer(names,[3,4],counts,masks)[0][0],names[0])
        masks, n = dosage(names, [(0,51,[(5,1500),(2,500)])])
        self.assertEqual(n,1)
        self.assertEqual(infer(names,[3,4],counts,masks)[0][0],names[1])

    def test_no_dosage_claim_on_short_sparse_or_missing_reference(self):
        names = ["DQB1*01:01:01:01","DQB1*01:01:01:02","DQB1*02:01:01:01"]
        for size, depth in [(25,10000),(81,5)]:
            self.assertEqual(dosage(names,[(0,size,[(1,depth),(2,0)])]),([0,0,0],0))
        masks,_ = dosage(names,[(0,81,[(1,3000),(2,1)])])
        self.assertFalse(masks[1] & 4)

    def test_conflicting_sites_do_not_force_a_genotype(self):
        names = ["C*01:01:01:01","C*01:01:01:02"]
        masks,_ = dosage(names,[(0,81,[(1,1000),(2,0)]),(1,81,[(1,0),(2,1000)])])
        self.assertEqual(infer(names,[3],{(1,2):100},masks)[0],[])

    def test_two_coding_groups_with_background_subtypes(self):
        import csv
        import hashlib
        import random
        import subprocess

        rng = random.Random(103)
        def dna(n):
            return "".join(rng.choices("ACTG", k=n))

        cds, intron = dna(500), dna(520)
        sequences = {}
        cli = [sys.executable, ROOT/"evapipe"]
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            with (d/"nuc").open("w") as nf, (d/"gen").open("w") as gf:
                for copy in range(2):
                    coding = cds if not copy else cds[:100] + dna(65) + cds[165:]
                    for subtype in range(2):
                        label = f"A*0{copy+1}:01:01:0{subtype+1}"
                        gap = list(intron)
                        pos = 105 + copy*220
                        if subtype:
                            gap[pos] = next(c for c in "ACGT" if c != gap[pos])
                        seq = coding[:250] + "".join(gap) + coding[250:]
                        sequences[copy, subtype] = seq
                        print(">"+label, coding, sep="\n", file=nf)
                        print(">"+label, seq, sep="\n", file=gf)
            digest = hashlib.sha256(sequences[0,0].encode()).hexdigest()
            (d/"introns").write_text("allele\tsha256\tintrons_1based_inclusive\n"
                                     f"A*01:01:01:01\t{digest}\t251-770\n")
            subprocess.run([*cli, "index", d/"nuc", "--genomic", d/"gen",
                            "--introns", d/"introns", "-o", d/"idx"], check=True)
            for case in range(4):
                truth = [(case >> i) & 1 for i in range(2)]
                with (d/"reads").open("w") as f:
                    for copy in range(2):
                        for i in range(12000):
                            s = sequences[copy, truth[copy] ^ (i % 200 == 0)]
                            off = rng.randrange(len(s)-150)
                            print(f"@{copy}_{i}", s[off:off+150], "+", "I"*150, sep="\n", file=f)
                subprocess.run([*cli, "genotype", "--fq", d/"reads", "-i", d/"idx",
                                "-o", d/"out", "-g", "A", "--fields", "4"], check=True)
                with (d/"out/evapipe_calls.tsv").open() as f:
                    row = next(csv.DictReader(f, delimiter="\t"))
                expected = [f"A*0{i+1}:01:01:0{truth[i]+1}" for i in range(2)]
                self.assertEqual(sorted([row["allele_1"], row["allele_2"]]), expected)
