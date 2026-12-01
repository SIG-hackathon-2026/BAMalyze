"""Alignment data embedded in the report for the genome viewer (igv.js).

The report can carry a slimmed-down copy of the BAM so the viewer shows reads as soon
as the page opens, without the user having to load the BAM and its index. For every
read that passes the same filters as the depth calculation only the alignment itself
is kept: position, CIGAR, flags, mapping quality, mate fields and read name.
Sequences, base qualities and tags are dropped. The viewer has no reference sequence
(only contig names and lengths), so it could not show bases or mismatches anyway, and
the coverage igv.js computes from these reads equals the depth in the report.

For a bacterial genome this is a few MB. Larger data sets are not embedded when they
exceed a size limit; the viewer then falls back to loading the BAM by drag and drop.
"""

import os
import tempfile
from collections.abc import Sequence
from dataclasses import dataclass

import pysam

BAI_MAX_CONTIG_LENGTH = 2**29 - 1
"""Longest contig a .bai index can address; longer contigs need a .csi index."""

_SIZE_CHECK_INTERVAL = 10_000
"""Check the output size every this many reads, so oversized data is abandoned early."""


@dataclass(frozen=True)
class ViewerAlignments:
    """A slimmed-down, coordinate-sorted BAM and its index, ready to embed.

    Attributes:
        bam: The BAM file contents.
        index: The index file contents.
        index_format: ``"bai"`` or ``"csi"``.
        reads: Number of alignments in the BAM.
    """

    bam: bytes
    index: bytes
    index_format: str
    reads: int

    @property
    def size(self) -> int:
        """Total size in bytes of the BAM and its index."""
        return len(self.bam) + len(self.index)


def build_viewer_alignments(
    bam_path: str,
    index_path: str,
    contigs: Sequence[str],
    exclude_flags: int,
    min_mapq: int,
    max_bytes: int,
) -> ViewerAlignments | None:
    """Build the slimmed-down BAM for the genome viewer.

    Args:
        bam_path: Path to the coordinate-sorted source BAM.
        index_path: Path to its index.
        contigs: Contigs whose reads are included.
        exclude_flags: Reads with any of these SAM flag bits set are left out.
        min_mapq: Reads with a lower mapping quality are left out.
        max_bytes: Size limit for BAM plus index.

    Returns:
        The alignments, or ``None`` when they would exceed *max_bytes*.
    """
    with pysam.AlignmentFile(bam_path, "rb", index_filename=index_path) as source:
        lengths = dict(zip(source.references, source.lengths, strict=True))
        header = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            # Same contigs in the same order, so reference ids can be copied unchanged.
            "SQ": [{"SN": name, "LN": length} for name, length in lengths.items()],
        }
        index_format = "csi" if any(lengths[c] > BAI_MAX_CONTIG_LENGTH for c in contigs) else "bai"
        wanted = set(contigs)
        with tempfile.TemporaryDirectory(prefix="bamalyze-igv-") as tmp:
            out_path = os.path.join(tmp, "viewer.bam")
            reads = 0
            with pysam.AlignmentFile(out_path, "wb", header=header) as out:
                # Header order keeps the output coordinate-sorted.
                for contig in (c for c in lengths if c in wanted):
                    for read in source.fetch(contig):
                        if read.flag & exclude_flags or read.mapping_quality < min_mapq:
                            continue
                        out.write(_slim_copy(read, out.header))
                        reads += 1
                        if reads % _SIZE_CHECK_INTERVAL == 0 and os.path.getsize(out_path) > max_bytes:
                            return None
            if index_format == "csi":
                pysam.index("-c", out_path)
            else:
                pysam.index(out_path)
            with open(out_path, "rb") as fh:
                bam_bytes = fh.read()
            with open(f"{out_path}.{index_format}", "rb") as fh:
                index_bytes = fh.read()

    alignments = ViewerAlignments(bam_bytes, index_bytes, index_format, reads)
    return alignments if alignments.size <= max_bytes else None


def _slim_copy(read: pysam.AlignedSegment, header: pysam.AlignmentHeader) -> pysam.AlignedSegment:
    """Copy of *read* without sequence, base qualities and tags."""
    slim = pysam.AlignedSegment(header)
    slim.query_name = read.query_name
    slim.flag = read.flag
    slim.reference_id = read.reference_id
    slim.reference_start = read.reference_start
    slim.mapping_quality = read.mapping_quality
    slim.cigartuples = read.cigartuples
    slim.next_reference_id = read.next_reference_id
    slim.next_reference_start = read.next_reference_start
    slim.template_length = read.template_length
    return slim
