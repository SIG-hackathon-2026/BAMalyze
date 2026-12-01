"""BAM file access: index discovery, header/index statistics and SAM flag handling."""

import os
from dataclasses import dataclass

import pysam

from bamalyze.errors import BamalyzeError

FLAG_PAIRED = 0x1
FLAG_PROPER_PAIR = 0x2
FLAG_UNMAP = 0x4
FLAG_SECONDARY = 0x100
FLAG_QCFAIL = 0x200
FLAG_DUP = 0x400
FLAG_SUPPLEMENTARY = 0x800

DEFAULT_EXCLUDE_FLAGS = FLAG_UNMAP | FLAG_SECONDARY | FLAG_QCFAIL | FLAG_DUP
"""Same default read filter as ``samtools depth`` (0x704)."""

_FLAG_NAMES: tuple[tuple[int, str], ...] = (
    (FLAG_UNMAP, "unmapped"),
    (FLAG_SECONDARY, "secondary"),
    (FLAG_QCFAIL, "QC-fail"),
    (FLAG_DUP, "duplicaten"),
    (FLAG_SUPPLEMENTARY, "supplementary"),
    (FLAG_PAIRED, "paired"),
    (FLAG_PROPER_PAIR, "proper pair"),
)

UNKNOWN_SORT_ORDER = "onbekend"


def default_exclude_flags(include_duplicates: bool) -> int:
    """Return the default exclusion mask, optionally keeping duplicate reads."""
    return DEFAULT_EXCLUDE_FLAGS & ~FLAG_DUP if include_duplicates else DEFAULT_EXCLUDE_FLAGS


def describe_flags(flags: int) -> list[str]:
    """Human-readable (Dutch) names of the well-known bits set in *flags*."""
    return [name for bit, name in _FLAG_NAMES if flags & bit]


def find_index(bam_path: str, index_path: str | None = None) -> str:
    """Locate the index belonging to *bam_path*.

    An explicit *index_path* must exist. Otherwise ``<bam>.bai``, ``<bam>.csi``,
    ``<stem>.bai`` and ``<stem>.csi`` are tried in that order.

    Raises:
        BamalyzeError: if no index can be found.
    """
    if index_path:
        if not os.path.exists(index_path):
            raise BamalyzeError(f"Index niet gevonden: {index_path}")
        return index_path
    stem = bam_path[:-4] if bam_path.lower().endswith(".bam") else bam_path
    for candidate in (bam_path + ".bai", bam_path + ".csi", stem + ".bai", stem + ".csi"):
        if os.path.exists(candidate):
            return candidate
    raise BamalyzeError(
        f"Geen index gevonden voor {bam_path}. Geef hem op met --index, of maak er een met:  samtools index {bam_path}"
    )


@dataclass(frozen=True)
class BamInfo:
    """Header and index information of a BAM file (no reads are read).

    Attributes:
        contig_lengths: Contig name -> length, in header order.
        index_stats: Contig name -> (mapped reads, unmapped reads) from the index.
        unplaced_unmapped: Unmapped reads without a coordinate.
        sort_order: The ``@HD SO`` header value, or ``"onbekend"``.
    """

    contig_lengths: dict[str, int]
    index_stats: dict[str, tuple[int, int]]
    unplaced_unmapped: int
    sort_order: str

    @property
    def total_mapped(self) -> int:
        """Mapped reads over all contigs, according to the index."""
        return sum(mapped for mapped, _ in self.index_stats.values())

    @property
    def total_unmapped(self) -> int:
        """Unmapped reads, including those without a coordinate."""
        return sum(unmapped for _, unmapped in self.index_stats.values()) + self.unplaced_unmapped

    def mapped_reads(self, contig: str) -> int:
        """Mapped reads on *contig* (0 when the index has no entry)."""
        return self.index_stats.get(contig, (0, 0))[0]


def read_bam_info(bam_path: str, index_path: str) -> BamInfo:
    """Read contig lengths, index statistics and sort order from a BAM file.

    Raises:
        BamalyzeError: if the index cannot be loaded.
    """
    with pysam.AlignmentFile(bam_path, "rb", index_filename=index_path) as bam:
        if not bam.has_index():
            raise BamalyzeError("Index kon niet geladen worden.")
        contig_lengths = dict(zip(bam.references, bam.lengths, strict=True))
        index_stats = {s.contig: (s.mapped, s.unmapped) for s in bam.get_index_statistics()}
        unplaced_unmapped = bam.nocoordinate
        try:
            sort_order = bam.header.to_dict().get("HD", {}).get("SO", UNKNOWN_SORT_ORDER)
        except Exception:  # malformed header: the sort order is informational only
            sort_order = UNKNOWN_SORT_ORDER
    return BamInfo(contig_lengths, index_stats, unplaced_unmapped, sort_order)
