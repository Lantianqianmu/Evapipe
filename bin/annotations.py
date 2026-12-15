"""Read allele-specific coding junctions and intron coordinates from IPD-IMGT/HLA."""

from hashlib import sha256
from itertools import accumulate
import re
from zipfile import ZipFile

RANGE = re.compile(rb"<?(\d+)\.\.>?(\d+)")


def intervals(text):
    return [(int(a) - 1, int(b)) for a, b in RANGE.findall(text)]


def annotations(path, panel):
    """Coordinates are zero-based, half-open. CDS joins may skip annotated exons."""
    with ZipFile(path) as archive, archive.open("hla.dat") as src:
        for line in src:
            if not line.startswith(b"DE   HLA-"):
                continue
            name = line.decode()[9:].split(",")[0].split()[0]
            if name.split("*")[0] not in panel:
                continue
            cds, exons, introns = [], [], []
            for line in src:
                if line.startswith(b"FT   CDS "):
                    location = line[21:].strip()
                    while location.endswith(b","):
                        location += next(src)[21:].strip()
                    cds = intervals(location)
                elif line.startswith(b"FT   exon "):
                    exons.extend(intervals(line))
                elif line.startswith(b"FT   intron "):
                    introns.extend(intervals(line))
                elif line.startswith((b"SQ ", b"//")):
                    break
            if not line.startswith(b"SQ "):
                continue
            parts = []
            for line in src:
                if line.startswith(b"//"):
                    break
                parts.extend(line.split()[:-1])
            seq = b"".join(parts).upper()
            for spans in (cds, exons):
                if spans:
                    coding = b"".join(seq[a:b] for a, b in spans)
                    ends = tuple(accumulate(b-a for a, b in spans))[:-1]
                    yield name, coding.decode(), ends, sha256(seq).hexdigest(), introns, seq, spans
                    if cds == exons:
                        break
