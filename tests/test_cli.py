import csv
import errno
import io
import json
from pathlib import Path
import runpy
import random
import subprocess
import sys
import tempfile
import unittest
from fixture_reference import reference
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]


class CommandLineTest(unittest.TestCase):
    def test_overwrite_without_hard_links_and_rollback(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(sys, "path", [str(ROOT / "bin"), *sys.path]),
            patch("os.link", side_effect=PermissionError(errno.EPERM, "no links")),
        ):
            import evapipe_output as output

            dest = Path(tmp)
            target = dest / "calls.tsv"
            target.write_text("original")
            for fail in (True, False):
                stage = dest / str(fail) / "stage"
                stage.mkdir(parents=True)
                (stage / target.name).write_text("updated")
                if fail:
                    (stage / "metrics.json").write_text("new")
                    replace = output.os.replace

                    def interrupt(source, path):
                        if path.name == "metrics.json":
                            raise OSError("publish interrupted")
                        replace(source, path)

                    with patch("os.replace", side_effect=interrupt), self.assertRaises(OSError):
                        output.publish(stage, dest)
                    self.assertEqual(target.read_text(), "original")
                else:
                    output.publish(stage, dest)
                    self.assertEqual(target.read_text(), "updated")

    def test_version_flags(self):
        help_text = subprocess.check_output([ROOT / "evapipe", "-h"], text=True)
        self.assertIn("-v, --version", help_text)
        for flag, output in [("-v", "1.0.0"), ("--version", "evapipe 1.0.0")]:
            self.assertEqual(
                subprocess.check_output([ROOT / "evapipe", flag], text=True).strip(),
                output,
            )

    def test_downloaded_index_uses_pinned_reference(self):
        commit = "a" * 40
        rng = random.Random(84)
        sequence = "".join(rng.choice("ACGT") for _ in range(240))
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(sys, "path", [str(ROOT / "bin"), *sys.path]),
        ):
            import evapipe_reference as ref

            dest = Path(tmp)
            (dest / "unrelated.txt").write_text("keep")
            base = f"{ref.RAW}/{commit}"
            local = dest / "local"
            reference(local, [("A*01:01:01", sequence, None)])
            responses = {ref.COMMITS + "Latest": json.dumps({"sha": commit}).encode()}
            for name in (ref.VERSION_FILE, ref.GENOMIC, ref.FASTA, ref.ANNOTATIONS):
                responses[f"{base}/{name}"] = (local / name).read_bytes()

            def open_mock(url, *, timeout):
                return io.BytesIO(responses[url])

            with (
                patch.object(ref, "urlopen", side_effect=open_mock) as request,
                patch.object(sys, "argv", ["evapipe-index", "-o", str(dest)]),
            ):
                runpy.run_path(str(ROOT / "bin/evapipe-index"), run_name="__main__")
            self.assertEqual([call.args[0] for call in request.call_args_list], list(responses))
            manifest = json.loads((dest / "manifest.json").read_text())
            self.assertEqual(manifest["imgt_version"], "3.70.0")
            self.assertEqual(manifest["imgt_commit"], commit)
            self.assertEqual(manifest["inputs"][0]["sha256"], ref.checksum(local / ref.FASTA))
            self.assertEqual(manifest["genomic"]["intron_annotations"],
                             ref.checksum(local / ref.ANNOTATIONS))
            self.assertEqual((dest / "unrelated.txt").read_text(), "keep")
    def test_local_reference_metadata_requires_matching_checksum(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(sys, "path", [str(ROOT / "bin"), *sys.path]),
        ):
            from evapipe_reference import checksum, local_release

            root = Path(tmp)
            fasta = root / "hla_nuc.fasta"
            fasta.write_text(">HLA-A*01:01:01\nACGT\n")
            (root / "release_version.txt").write_text("# version: IPD-IMGT/HLA 3.70.0\n")
            self.assertEqual(local_release(fasta, checksum(fasta)), {})
            (root / "md5checksum.txt").write_text(
                f"MD5 (hla_nuc.fasta) = {checksum(fasta, 'md5')}\n"
            )
            self.assertEqual(local_release(fasta, checksum(fasta)), {"imgt_version": "3.70.0"})
            fasta.write_text(">HLA-A*01:01:01\nTGCA\n")
            self.assertEqual(local_release(fasta, checksum(fasta)), {})

    def test_genotyping_and_atomic_pair_failure(self):
        rng = random.Random(194)
        seq = "".join(rng.choice("ACGT") for _ in range(320))
        alt = seq[:150] + ("A" if seq[150] != "A" else "G") + seq[151:]
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            fa = reference(d, [("A*01:01:01", seq, None), ("A*02:01:01", alt, None)])

            def cmd(*args, ok=True):
                return subprocess.run(
                    [ROOT / "evapipe", *args], check=ok, capture_output=True, text=True
                )

            idx = d / "index"
            idx.mkdir()
            (idx / "unrelated.txt").write_text("keep")
            cmd("index", fa, "-o", idx, "--imgt-version", "3.70.0")
            manifest = (idx / "manifest.json").read_bytes()
            self.assertEqual(json.loads(manifest)["genes"], ["A"])
            self.assertEqual(json.loads(manifest)["imgt_version"], "3.70.0")
            unrelated = idx / "unrelated.txt"
            self.assertNotEqual(cmd("index", unrelated, "-o", idx, ok=False).returncode, 0)
            self.assertEqual((idx / "manifest.json").read_bytes(), manifest)
            self.assertEqual(unrelated.read_text(), "keep")
            r1, r2 = d / "r1.fq", d / "r2.fq"
            with r1.open("w") as a, r2.open("w") as b:
                for i in range(80):
                    allele = seq if i % 2 else alt
                    seq1, seq2 = (
                        allele[60:210],
                        allele[110:260].translate(str.maketrans("ACGT", "TGCA"))[::-1],
                    )
                    for f, read, mate in [(a, seq1, 1), (b, seq2, 2)]:
                        f.write(f"@r{i}/{mate}\n{read}\n+\n" + "I" * len(read) + "\n")
            dest = d / "out"
            for bad in [("--fq", r1, r2), ("--fq", r1, "-2", r2), ("-1", r1)]:
                self.assertEqual(cmd("genotype", "--gdna", *bad, "-i", idx, "-o", dest, ok=False).returncode, 2)
            cmd("genotype", "--gdna", "--fq", r1, "-g", "A", "-i", idx, "-o", dest)
            cmd("genotype", "--gdna", "-1", r1, "-2", r2, "-g", "A", "-i", idx, "-o", dest)
            with (dest / "evapipe_calls.tsv").open() as f:
                row = next(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(
                {row["allele_1"], row["allele_2"]}, {"A*01:01:01", "A*02:01:01"}
            )
            self.assertEqual(list(row), "sample gene allele_1 allele_2 coding_allele_1 "
                             "coding_allele_2 score unique_reads_1 unique_reads_2".split())
            self.assertEqual(float(row["score"]), 100)
            self.assertEqual((row["unique_reads_1"], row["unique_reads_2"]), ("40", "40"))
            with (dest / "alignment.tsv").open() as f:
                self.assertEqual(
                    sum(
                        r["status"] == "ASSIGNED"
                        for r in csv.DictReader(f, delimiter="\t")
                    ),
                    80,
                )
            self.assertEqual(json.loads((dest / "metrics.json").read_text())["version"], "1.0.0")
            self.assertEqual(json.loads((dest / "metrics.json").read_text())["imgt_version"], "3.70.0")
            (dest / "unrelated.txt").write_text("keep")
            cmd("genotype", "--gdna", "-1", r1, "-2", r2, "-g", "A", "-i", idx, "-o", dest, "-s", "S")
            self.assertEqual(
                {p.name for p in dest.glob("S_*")},
                {"S_evapipe_calls.tsv", "S_alignment.tsv", "S_alternative_calls.tsv", "S_metrics.json"},
            )
            cmd("genotype", "--gdna", "-1", r1, "-2", r2, "-g", "A", "-i", idx, "-o", dest, "--sample", "T")
            previous = {path.name: path.read_bytes() for path in dest.iterdir()}
            r2.write_text(r2.read_text().replace("@r0/2", "@different/2"))
            self.assertNotEqual(
                cmd("genotype", "--gdna", "-1", r1, "-2", r2, "-g", "A", "-i", idx, "-o", dest, "-s", "S", ok=False).returncode,
                0,
            )
            self.assertEqual({path.name: path.read_bytes() for path in dest.iterdir()}, previous)
            r2.write_text(r2.read_text().replace("@different/2", "@r0/2"))
            cmd(
                "genotype", "--gdna", "-1", r1, "-2", r2, "-g", "A", "-i", idx, "-o", dest,
                "-s", "S", "--calls-only",
            )
            self.assertFalse((dest / "S_alignment.tsv").exists())
            self.assertEqual((dest / "T_alignment.tsv").read_bytes(),
                             previous["T_alignment.tsv"])
            r2.write_text(r2.read_text().replace("@r0/2", "@different/2"))
            dest = d / "broken"
            self.assertNotEqual(
                cmd(
                    "genotype", "--gdna",
                    "-1",
                    r1,
                    "-2",
                    r2,
                    "-g",
                    "A",
                    "-i",
                    idx,
                    "-o",
                    dest,
                    ok=False,
                ).returncode,
                0,
            )
            self.assertFalse(dest.exists())
