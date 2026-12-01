import os
import stat
import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from bamalyze.bam import read_references
from bamalyze.depth import MAX_BINS, bin_depth_rows, calculate_depth


class DepthBinTests(unittest.TestCase):
    def test_bin_limit_and_partial_final_bin(self) -> None:
        for length in (MAX_BINS, MAX_BINS + 1):
            with self.subTest(length=length):
                rows = (
                    f"contig\t{position}\t{1 if position == length else 120 if position == 2 else 0}\n"
                    for position in range(1, length + 1)
                )
                bins = bin_depth_rows(rows, "contig", length)
                self.assertEqual(bins.end[-1], length)
                self.assertEqual(bins.start[-1], length)
                self.assertEqual(bins.minimum[-1], 1)
                if length == MAX_BINS:
                    self.assertEqual(len(bins.start), MAX_BINS)
                    self.assertEqual(bins.maximum[:2], [0, 120])
                else:
                    self.assertEqual(len(bins.start), 2_501)
                    self.assertEqual(bins.minimum[0], 0)
                    self.assertEqual(bins.maximum[0], 120)

    def test_invalid_depth_rows_are_rejected(self) -> None:
        first_row = "contig\t1\t0\n"
        for rows in (
            [first_row],
            [first_row, "contig\t2\n"],
            [first_row, "contig\t2\t-1\n"],
            [first_row, "contig\t3\t0\n"],
            [first_row, "other\t2\t0\n"],
            [first_row, "contig\t2\t0\n", "contig\t3\t0\n"],
        ):
            with (
                self.subTest(rows=rows),
                self.assertRaisesRegex(
                    ValueError, "Unexpected depth output for 'contig'"
                ),
            ):
                bin_depth_rows(rows, "contig", 2)


class DepthTests(unittest.TestCase):
    def setUp(self) -> None:
        self.directory = Path(self.enterContext(TemporaryDirectory()))
        self.bam = self.directory / "reads.bam"
        indexes = self.directory / "indexes"
        indexes.mkdir()
        self.bai = indexes / "custom.bai"
        self.output = self.directory / "depth.html"

        header = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [
                {"SN": "contig_1", "LN": 10},
                {"SN": "contig_1:2-3", "LN": 6},
                {"SN": "uncovered", "LN": 4},
            ],
        }
        with pysam.AlignmentFile(str(self.bam), "wb", header=header) as bam:
            for name, reference, start, cigar, sequence, flag in [
                ("deletion", 0, 1, "2M1D2M", "AAAA", 0),
                ("overlap", 0, 4, "3M", "CCC", 0),
                ("duplicate", 0, 6, "2M", "GG", 1024),
                ("skip", 1, 0, "1M1N1M", "TT", 0),
            ]:
                read = pysam.AlignedSegment()
                read.query_name = name
                read.reference_id = reference
                read.reference_start = start
                read.cigarstring = cigar
                read.query_sequence = sequence
                read.flag = flag
                bam.write(read)
        pysam.index("-o", str(self.bai), str(self.bam))

    def run_cli(
        self, bam: Path, bai: Path, output: Path
    ) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["bamalyze", str(bam), str(bai), "--output", str(output)],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )

    def test_exact_depth_for_each_contig(self) -> None:
        references = read_references(self.bam, self.bai)
        self.assertEqual(
            references, [("contig_1", 10), ("contig_1:2-3", 6), ("uncovered", 4)]
        )
        datasets = calculate_depth(self.bam, self.bai, references)
        expected = [[0, 1, 1, 0, 2, 2, 1, 0, 0, 0], [1, 0, 1, 0, 0, 0], [0, 0, 0, 0]]
        for (_, length), data, depths in zip(
            references, datasets, expected, strict=True
        ):
            self.assertEqual(data.start, list(range(1, length + 1)))
            self.assertEqual(data.start, data.end)
            self.assertEqual(data.minimum, depths)
            self.assertEqual(data.maximum, depths)

    def test_cli_writes_self_contained_html(self) -> None:
        result = self.run_cli(self.bam, self.bai, self.output)
        self.assertEqual(result.returncode, 0, result.stderr)
        html = self.output.read_text(encoding="utf-8")
        for text in (
            "Bokeh",
            "Genomic position",
            "Sequencing depth",
            "contig_1:2-3",
            "uncovered",
        ):
            self.assertIn(text, html)
        self.assertNotRegex(html, r"<script\b[^>]*\bsrc\s*=")

    def test_invalid_inputs_leave_no_html(self) -> None:
        invalid = self.directory / "invalid"
        invalid.write_bytes(b"invalid")
        truncated_index = self.directory / "truncated.bai"
        truncated_index.write_bytes(self.bai.read_bytes()[:8])
        for bam, bai, error in [
            (self.directory / "missing.bam", self.bai, "BAM is missing"),
            (self.bam, self.directory / "missing.bai", "BAI is missing"),
            (invalid, self.bai, "Cannot open BAM"),
            (self.bam, invalid, "Invalid BAI"),
            (self.bam, truncated_index, "Cannot open BAM"),
        ]:
            with self.subTest(bam=bam, bai=bai):
                result = self.run_cli(bam, bai, self.output)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)
                self.assertFalse(self.output.exists())

    def test_index_for_bam_with_different_reference_count_is_rejected(self) -> None:
        other_bam = self.directory / "other.bam"
        other_bai = other_bam.with_suffix(".bai")
        header = {"SQ": [{"SN": "other", "LN": 10}]}
        with pysam.AlignmentFile(str(other_bam), "wb", header=header):
            pass
        pysam.index("-o", str(other_bai), str(other_bam))

        result = self.run_cli(self.bam, other_bai, self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("different numbers of reference sequences", result.stderr)
        self.assertFalse(self.output.exists())

    @unittest.skipUnless(os.name == "posix", "requires POSIX file permissions")
    def test_unreadable_inputs_leave_no_html(self) -> None:
        for path in (self.bam, self.bai):
            with self.subTest(path=path):
                permissions = stat.S_IMODE(path.stat().st_mode)
                path.chmod(0)
                try:
                    if os.access(path, os.R_OK):
                        self.skipTest(
                            "current user can read files regardless of permissions"
                        )
                    result = self.run_cli(self.bam, self.bai, self.output)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("Permission denied", result.stderr)
                    self.assertIn(str(path), result.stderr)
                    self.assertFalse(self.output.exists())
                finally:
                    path.chmod(permissions)

    def test_invalid_output_and_existing_html(self) -> None:
        invalid_output = self.directory / "missing" / "depth.html"
        result = self.run_cli(self.bam, self.bai, invalid_output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(str(invalid_output), result.stderr)
        self.assertFalse(invalid_output.exists())

        self.output.write_text("existing report", encoding="utf-8")
        result = self.run_cli(self.bam, self.bai, self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Output already exists", result.stderr)
        self.assertEqual(self.output.read_text(encoding="utf-8"), "existing report")


if __name__ == "__main__":
    unittest.main()
