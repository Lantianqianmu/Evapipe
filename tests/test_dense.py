import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

from fixture_reference import reference

ROOT = Path(__file__).resolve().parents[1]
RC = str.maketrans("ACGT","TGCA")


def words(seq):
    valid = (seq[i:i+51] for i in range(len(seq)-50))
    return {min(s,s.translate(RC)[::-1]) for s in valid if set(s)<=set("ACGT")}


class WholeSequence(unittest.TestCase):
    def test_every_offset_including_ends_introns_and_unknown_bases(self):
        rng = random.Random(131)
        seq = "".join(rng.choices("ACGT",k=2600))
        seq = seq[:611]+"N"+seq[612:]
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            archive = reference(d,[("A*10:01:01",seq,(102,2471))])
            index = d/"idx"
            cli = [sys.executable,ROOT/"evapipe"]
            subprocess.run([*cli,"index",archive,"-o",index],check=True)
            meta = json.loads((index/"manifest.json").read_text())
            self.assertEqual(meta["step"],1)
            for mode,ref in [("gdna",seq),("cdna",seq[:102]+seq[2471:])]:
                expected = words(ref)
                actual = {line.split()[0] for line in (index/(mode+".tsv")).read_text().splitlines()}
                self.assertEqual(expected,{min(s,s.translate(RC)[::-1]) for s in actual})
                self.assertEqual(meta["coverage"][mode]["distinct_words"],len(expected))
            fq = d/"reads"
            with fq.open("w") as f:
                for i,start in enumerate((0,1,76,830,1421,2470,len(seq)-51)):
                    s = seq[start:start+51]
                    if i%2:
                        s = s.translate(RC)[::-1]
                    f.write(f"@{i}\n{s}\n+\n{'I'*51}\n")
            subprocess.run([*cli,"genotype","--gdna","--fq",fq,"-i",index,
                            "-g","A","-o",d/"out"],check=True)
            self.assertEqual((d/"out/alignment.tsv").read_text().count("ASSIGNED"),7)

    def test_gdna_keeps_both_utr_sequences(self):
        from hashlib import md5
        from zipfile import ZipFile
        rng = random.Random(493)
        seq = "".join(rng.choices("ACGT",k=1400))
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            archive = reference(d,[("A*01:01:01",seq,None)])
            (d/"hla_nuc.fasta").write_text(">A*01:01:01\n"+seq[510:810]+"\n")
            with ZipFile(d/"hla.dat.zip","w") as z:
                z.writestr("hla.dat","DE   HLA-A*01:01:01, synthetic\n"
                           "FT   CDS             511..810\nSQ   Sequence\n"
                           f"     {seq.lower()} 1400\n//\n")
            with (d/"md5checksum.txt").open("w") as out:
                for name in ("hla_gen.fasta.zip","hla_nuc.fasta","hla.dat.zip"):
                    checksum = md5((d/name).read_bytes(),usedforsecurity=False).hexdigest()
                    print(f"MD5 ({name}) = {checksum}",file=out)
            subprocess.run([sys.executable,ROOT/"evapipe","index",archive,"-o",d/"idx"],check=True)
            for mode,expected in [("gdna",seq),("cdna",seq[510:810])]:
                actual = {line.split()[0] for line in (d/"idx"/(mode+".tsv")).read_text().splitlines()}
                self.assertEqual(words(expected),{min(s,s.translate(RC)[::-1]) for s in actual})
