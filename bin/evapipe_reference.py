"""IPD-IMGT/HLA download and reference provenance."""

import gzip
import hashlib
import json
import re
import shutil
from http.client import IncompleteRead
from zipfile import BadZipFile, ZipFile
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

COMMITS = "https://api.github.com/repos/ANHIG/IMGTHLA/commits/"
RAW = "https://raw.githubusercontent.com/ANHIG/IMGTHLA"
FASTA = "hla_nuc.fasta"
VERSION_FILE = "release_version.txt"
VERSION = r"[0-9]+\.[0-9]+\.[0-9]+(?:[-+][A-Za-z0-9.-]+)?"
GENOMIC = "hla_gen.fasta.zip"
ANNOTATIONS = "hla.dat.zip"
# Official release files may be distributed without the release metadata.
KNOWN_RELEASES = {
    digest: ("3.66.0", "b2055ea33ef464781b9e8ecab20b275b6704f878")
    for digest in (
        "509dd60b30666e70b217ec499f10d27a575427c5015da601e0ac5269182840fd",
        "60620c7ea1878add5eb413c69c16d936c63b5317fa268d3f613373674cd9ad55",
        "892f8b2ff4a553e993ec78b2cc3ac89e63934b3a2e4895748d5777fb39863c36",
    )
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


def download(url, dest):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=45) as src, dest.open("wb") as dst:
                shutil.copyfileobj(src, dst)
                expected = getattr(src, "headers", {}).get("Content-Length")
                if expected and dst.tell() != int(expected):
                    raise ConnectionError(f"incomplete download of {dest.name}")
            if dest.suffix == ".zip":
                with ZipFile(dest) as archive:
                    if archive.testzip():
                        raise BadZipFile(f"damaged download of {dest.name}")
            return dest
        except HTTPError as exc:
            if exc.code < 500 or attempt == 2:
                raise
        except (URLError, TimeoutError, ConnectionError, IncompleteRead, BadZipFile):
            if attempt == 2:
                raise


def download_reference(out, version=None):
    ref = version.replace(".", "") if version else "Latest"
    info = download(COMMITS + ref, out / "commit.json")
    commit = json.loads(info.read_bytes()).get("sha", "")
    info.unlink()
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("invalid IPD-IMGT/HLA commit")
    base = f"{RAW}/{commit}"
    metadata = download(f"{base}/{VERSION_FILE}", out / VERSION_FILE)
    release = parse_version(metadata.read_text())
    if not release or version and version != release:
        raise ValueError(f"expected IPD-IMGT/HLA {ref}, received {release}")
    return release, commit


def fetch(out, name, commit):
    url = f"{RAW}/{commit}/{name}"
    return download(url, out / name)


def reference_files(out, archive, version):
    """Resolve genomic FASTA, coding FASTA and feature table from one release."""
    local = local_release(archive, checksum(archive)) if archive else {}
    known = local.get("imgt_version")
    if version and known and version != known:
        raise ValueError("requested version conflicts with the genomic archive")
    paths = []
    for name in (FASTA, ANNOTATIONS):
        path = archive.with_name(name) if archive else None
        if known and path.is_file() and local_release(path, checksum(path)).get("imgt_version") == known:
            paths.append(path)
        else:
            paths.append(None)
    if known and all(paths):
        return *paths, archive, local
    commit = local.get("imgt_commit")
    if not commit:
        version, commit = download_reference(out, known or version)
    if not archive:
        archive = fetch(out, GENOMIC, commit)
    elif not known:
        sums = fetch(out, "md5checksum.txt", commit).read_text()
        if f"MD5 ({GENOMIC}) = {checksum(archive, 'md5')}" not in sums:
            raise ValueError("archive does not match this release. Specify its --imgt-version")
    coding = paths[0] or fetch(out, FASTA, commit)
    dat = paths[1] or fetch(out, ANNOTATIONS, commit)
    return coding, dat, archive, dict(imgt_version=known or version, imgt_commit=commit)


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
            genome = manifest.get("genomic", {})
            hashes = {item["name"]: item["sha256"] for item in manifest.get("inputs", [])}
            hashes[GENOMIC] = genome.get("sha256")
            hashes[ANNOTATIONS] = genome.get("intron_annotations")
            if hashes.get(path.name) == sha256:
                provenance = dict(imgt_version=version)
                commit = manifest.get("imgt_commit")
                if isinstance(commit, str) and re.fullmatch("[0-9a-f]{40}", commit):
                    provenance["imgt_commit"] = commit
                return provenance
    return {}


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
