"""Build tiny, self-contained reference releases for command-line tests."""

from hashlib import md5
from zipfile import ZipFile


def reference(root, records):
    root.mkdir(exist_ok=True)
    genomic, coding, features = [], [], []
    for name, seq, intron in records:
        cds, location, gap = seq, f"1..{len(seq)}", ""
        if intron:
            a, b = intron
            cds = seq[:a] + seq[b:]
            location = f"join(1..{a},\n                     {b+1}..{len(seq)})"
            gap = f"FT   intron          {a+1}..{b}\n"
        genomic.append(f">{name}\n{seq}\n")
        coding.append(f">{name}\n{cds}\n")
        features.append(f"DE   HLA-{name}, synthetic\nFT   CDS             {location}\n"
                        f"{gap}SQ   Sequence\n     {seq} {len(seq)}\n//\n")
    (root / "hla_nuc.fasta").write_text("".join(coding))
    for name, content in [("hla_gen.fasta", genomic), ("hla.dat", features)]:
        with ZipFile(root / (name + ".zip"), "w") as archive:
            archive.writestr(name, "".join(content))
    (root / "release_version.txt").write_text("# version: IPD-IMGT/HLA 3.70.0\n")
    with (root / "md5checksum.txt").open("w") as sums:
        for name in ["hla_gen.fasta.zip", "hla_nuc.fasta", "hla.dat.zip"]:
            digest = md5((root / name).read_bytes(), usedforsecurity=False).hexdigest()
            print(f"MD5 ({name}) = {digest}", file=sums)
    return root / "hla_gen.fasta.zip"
