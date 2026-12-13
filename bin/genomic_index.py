"""Shared panel-wide genomic flanks and independently annotated intron controls."""

import hashlib
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

from evapipe_reference import records

PANEL = "A B C DPA1 DPB1 DQA1 DQB1 DRB1 DRB3 DRB4 DRB5".split()
INTRONS = Path(__file__).resolve().parents[1] / "data/introns.tsv"


def build_genomic(path, out, scanner, annotation=INTRONS):
    templates = {}
    with annotation.open() as src:
        next(src)
        for line in src:
            name, digest, spans = line.split()
            templates[name] = digest, spans
    with tempfile.TemporaryDirectory(dir=out.parent) as directory:
        tmp = Path(directory)
        source = path
        if zipfile.is_zipfile(path):
            source = tmp / "hla_gen.fasta"
            with zipfile.ZipFile(path) as archive:
                if source.name not in archive.namelist():
                    raise ValueError("expected hla_gen.fasta in genomic archive")
                with archive.open(source.name) as src, source.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
        sequences = tmp / "sequences.tsv"
        controls = {}
        with sequences.open("w") as dst, (tmp / "bg.fa").open("w") as bg:
            for name, seq in records(source):
                gene = name.split("*")[0]
                print(">" + (gene if gene in PANEL else "other"), seq, sep="\n", file=bg)
                print(":".join(name.split(":")[:3]), seq, sep="\t", file=dst)
                if name in templates and gene not in controls:
                    digest, spans = templates[name]
                    if hashlib.sha256(seq.encode()).hexdigest() != digest:
                        continue
                    probes = []
                    for span in spans.split(","):
                        start, end = map(int, span.split("-"))
                        if not 1 <= start <= end <= len(seq):
                            raise ValueError(f"invalid intron interval for {name}")
                        for i in range(start-1, end-24, 25):
                            word = seq[i:i+25]
                            if not set(word) - set("ACGT"):
                                probes.append(word)
                    if probes:
                        controls[gene] = probes
        with (out / "genomic.tsv").open("w") as profiles:
            subprocess.run([scanner, "flanks", out / "markers.tsv", sequences,
                            out / "flanks.tsv"], stdout=profiles, check=True)
        raw = tmp / "controls.tsv"
        with raw.open("w") as dst:
            idx = 0
            for gene, probes in controls.items():
                for word in dict.fromkeys(probes):
                    idx += 1
                    print(word, gene, idx, sep="\t", file=dst)
        if controls:
            subprocess.run([scanner, "screen", raw, tmp / "bg.fa", tmp / "loci"], check=True)
        with (out / "introns.tsv").open("w") as dst:
            if controls:
                with (tmp / "loci").open() as src:
                    for line in src:
                        if int(line.split()[-1]).bit_count() == 1:
                            dst.write(line)


def prepare(index, meta, tmp, scanner):
    """Reuse an annotated index or upgrade a legacy archive in temporary storage."""
    from evapipe_reference import checksum
    name = meta.get("stored", meta.get("name"))
    if not name or Path(name).name != name or not (index / name).is_file():
        return index, None, False
    source = index / name
    if checksum(source) != meta.get("sha256"):
        raise ValueError("genomic reference checksum differs from the index manifest")
    if meta.get("panel_flanks"):
        if not (index / "introns.tsv").is_file():
            raise ValueError("missing introns.tsv, rebuild the genomic index")
        return index, source, True
    staged = tmp / "panel"
    staged.mkdir()
    for name in ("markers.tsv", "phase.tsv", "profiles.tsv.gz", "catalog.tsv", "manifest.json"):
        shutil.copyfile(index / name, staged / name)
    build_genomic(source, staged, scanner)
    return staged, source, True
