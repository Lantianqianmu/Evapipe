"""Shared locus order and genomic archive metadata."""

PANEL = "A B C DPA1 DPB1 DQA1 DQB1 DRB1 DRB3 DRB4 DRB5".split()


def prepare(index, meta):
    """Locate the matching archive for the indexed panel."""
    from evapipe_reference import checksum
    if not meta:
        return None
    source = index / meta["stored"]
    if checksum(source) != meta["sha256"]:
        raise ValueError("missing genomic index or checksum mismatch, rebuild the index")
    return source
