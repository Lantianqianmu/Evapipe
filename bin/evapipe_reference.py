"""IPD-IMGT/HLA download and reference provenance."""

import gzip
import hashlib
import json
import re
import shutil
from urllib.request import urlopen

LATEST = "https://api.github.com/repos/ANHIG/IMGTHLA/commits/Latest"
RAW = "https://raw.githubusercontent.com/ANHIG/IMGTHLA"
FASTA = "hla_nuc.fasta"
VERSION_FILE = "release_version.txt"
VERSION = r"[0-9]+\.[0-9]+\.[0-9]+(?:[-+][A-Za-z0-9.-]+)?"
# Verified against the upstream FASTA at the pinned commit, including the bytes
# used by legacy Evapipe indexes.
KNOWN_RELEASES = {
    "892f8b2ff4a553e993ec78b2cc3ac89e63934b3a2e4895748d5777fb39863c36": (
        "3.66.0",
        "d972ae287948dc2e5468a40ff3b3d27227541189",
    ),
}


def checksum(path, algorithm="sha256"):
    digest = hashlib.new(algorithm, usedforsecurity=algorithm != "md5")
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_version(metadata):
    match = re.search(rf"^# version: IPD-IMGT/HLA ({VERSION})\s*$", metadata, re.M)
    return match[1] if match else None


def download_reference(out):
    with urlopen(LATEST, timeout=60) as response:
        commit = json.load(response).get("sha", "")
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("IPD-IMGT/HLA Latest returned an invalid commit")
    base = f"{RAW}/{commit}"
    with urlopen(f"{base}/{VERSION_FILE}", timeout=60) as response:
        metadata = response.read()
    version = parse_version(metadata.decode("utf-8"))
    if not version:
        raise ValueError("cannot identify the downloaded IPD-IMGT/HLA release version")
    fasta = out / FASTA
    url = f"{base}/{FASTA}"
    with urlopen(url, timeout=60) as response, fasta.open("wb") as stream:
        shutil.copyfileobj(response, stream)
    (out / VERSION_FILE).write_bytes(metadata)
    return fasta, dict(imgt_version=version, imgt_commit=commit, url=url)


def local_release(path, sha256):
    if sha256 in KNOWN_RELEASES:
        version, commit = KNOWN_RELEASES[sha256]
        return dict(imgt_version=version, imgt_commit=commit)
    # Official distributions supply the same root metadata for copies in fasta/.
    root = path.parent
    if not (root / VERSION_FILE).is_file() and root.name == "fasta":
        root = root.parent
    metadata = root / VERSION_FILE
    if not metadata.is_file():
        return {}
    version = parse_version(metadata.read_text(encoding="utf-8", errors="replace"))
    if not version:
        return {}
    checksums = root / "md5checksum.txt"
    if checksums.is_file():
        match = re.search(
            rf"^MD5 \({re.escape(path.name)}\) = ([0-9a-fA-F]{{32}})\s*$",
            checksums.read_text(encoding="utf-8", errors="replace"),
            re.M,
        )
        if match and checksum(path, "md5") == match[1].lower():
            return dict(imgt_version=version)
        return {}

    manifest_path = root / "manifest.json"
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (UnicodeError, ValueError):
            return {}
        if isinstance(manifest, dict) and manifest.get("imgt_version") == version:
            download = manifest.get("download")
            if (
                isinstance(download, dict)
                and download.get("fasta") == path.name
                and download.get("sha256") == sha256
            ):
                provenance = dict(imgt_version=version)
                commit = manifest.get("imgt_commit")
                if isinstance(commit, str) and re.fullmatch("[0-9a-f]{40}", commit):
                    provenance["imgt_commit"] = commit
                return provenance
    return {}


def reference_release(inputs):
    primary = [entry for entry in inputs if not entry.get("decoy")]
    if not primary:
        return dict(imgt_version="unknown")
    releases = [
        KNOWN_RELEASES.get(entry.get("sha256"), (None, None))
        for entry in primary
    ]
    versions = {
        entry.get("imgt_version", inferred[0])
        for entry, inferred in zip(primary, releases)
    }
    commits = {
        entry.get("imgt_commit", inferred[1])
        for entry, inferred in zip(primary, releases)
    }
    version = next(iter(versions)) if len(versions) == 1 else None
    commit = next(iter(commits)) if len(commits) == 1 else None
    provenance = dict(imgt_version=version or "unknown")
    if commit:
        provenance["imgt_commit"] = commit
    return provenance


def download_genomic(out, commit):
    name = "hla_gen.fasta.zip"
    url = f"{RAW}/{commit}/{name}"
    with urlopen(url, timeout=90) as response, (out / name).open("wb") as stream:
        shutil.copyfileobj(response, stream)
    return out / name, url


NAME = re.compile(
    r"(?:^|[\s|])(?:HLA-)?([A-Z][A-Z0-9-]*\*\d+(?::\d+)*[A-Z]?)(?=[\s|,]|$)"
)


def records(path):
    with path.open("rb") as f:
        zipped = f.read(2) == b"\x1f\x8b"
    with (gzip.open if zipped else open)(path, "rt", encoding="ascii") as stream:
        name = None
        parts = []
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if not parts:
                        raise ValueError(f"empty FASTA record: {name}")
                    yield name, "".join(parts)
                m = NAME.search(line[1:])
                if not m:
                    raise ValueError(f"missing IMGT allele designation: {line[:100]}")
                name, parts = m[1], []
            else:
                seq = line.upper().replace("-", "").replace(".", "")
                if name is None or not re.fullmatch("[ACGTRYMKSWBDHVN]*", seq):
                    raise ValueError("expected nucleotide FASTA with IMGT allele names")
                if seq:
                    parts.append(seq)
        if not parts:
            raise ValueError("empty final FASTA record")
        yield name, "".join(parts)
