"""Extract reference-specific intron control templates from one IPD-IMGT/HLA release."""

import argparse
import hashlib
import re
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from genomic_index import PANEL


def templates(root):
    with zipfile.ZipFile(root / "hla_gen.fasta.zip") as archive:
        fasta = archive.read("hla_gen.fasta").decode()
    sequences = {r.split()[1]: "".join(r.splitlines()[1:]) for r in fasta.split(">")[1:]}
    spans = defaultdict(list)
    with zipfile.ZipFile(root / "hla.dat.zip") as archive, archive.open("hla.dat") as data:
        name = None
        for line in data:
            if line.startswith(b"ID "):
                name = None
            elif line.startswith(b"DE   HLA-"):
                name = line.decode()[9:].split(",")[0].split()[0]
            elif name in sequences and line.startswith(b"FT   intron "):
                match = re.fullmatch(rb"FT   intron\s+(\d+)\.\.(\d+)\s*", line)
                if match:
                    spans[name].append(tuple(map(int, match.groups())))

    def priority(n):
        return (-len(spans[n]), n[-1].isalpha(), ":01:01" not in n, -len(sequences[n]), n)

    for gene in PANEL:
        families = set()
        for name in sorted((n for n in spans if n.startswith(gene + "*")), key=priority):
            family = name.split(":")[0]
            intervals = spans[name]
            if family in families or len(intervals) < 2:
                continue
            if not all(1 <= a <= b <= len(sequences[name]) for a, b in intervals):
                continue
            families.add(family)
            yield (name, hashlib.sha256(sequences[name].encode()).hexdigest(),
                   ",".join(f"{a}-{b}" for a, b in intervals))
            if len(families) == 8:
                break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path, help="directory with hla_gen.fasta.zip and hla.dat.zip")
    args = parser.parse_args()
    print("allele", "sha256", "introns_1based_inclusive", sep="\t")
    for entry in templates(args.release):
        print(*entry, sep="\t")
