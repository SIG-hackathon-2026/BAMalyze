"""Target regions: BED parsing and interval merging."""

import gzip
import logging
from collections.abc import Mapping, Sequence
from typing import NamedTuple

from bamalyze.errors import BamalyzeError

logger = logging.getLogger(__name__)


class Region(NamedTuple):
    """A half-open genomic interval ``[start, end)`` with a display name."""

    start: int
    end: int
    name: str


def read_bed(path: str, contig_lengths: Mapping[str, int]) -> dict[str, list[Region]]:
    """Read a (optionally gzipped) BED file.

    Regions are clipped to the contig length; empty regions and comment/``track``/
    ``browser`` lines are skipped. Regions on contigs not in *contig_lengths* are
    ignored with a warning.

    Returns:
        Contig name -> regions sorted by start.

    Raises:
        BamalyzeError: on a malformed line, or when no usable region remains.
    """
    regions: dict[str, list[Region]] = {}
    unknown: set[str] = set()
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line_no, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                fields = line.split()
            if len(fields) < 3:
                raise BamalyzeError(f"{path}:{line_no}: verwacht minstens 3 kolommen (chrom start end)")
            chrom = fields[0]
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                raise BamalyzeError(f"{path}:{line_no}: start/end zijn geen gehele getallen") from None
            if chrom not in contig_lengths:
                unknown.add(chrom)
                continue
            start, end = max(0, start), min(end, contig_lengths[chrom])
            if end <= start:
                continue
            name = fields[3] if len(fields) > 3 and fields[3] else f"{chrom}:{start + 1}-{end}"
            regions.setdefault(chrom, []).append(Region(start, end, name))

    if unknown:
        _warn_unknown_contigs(unknown, contig_lengths)
    if not regions:
        raise BamalyzeError("Geen bruikbare regio's in het BED-bestand voor de geselecteerde contigs.")
    for contig_regions in regions.values():
        contig_regions.sort()
    return regions


def _warn_unknown_contigs(unknown: set[str], contig_lengths: Mapping[str, int]) -> None:
    """Log BED contigs missing from the BAM, hinting at a ``chr`` prefix mismatch."""
    examples = ", ".join(sorted(unknown)[:5])
    first_contig = next(iter(contig_lengths))
    hint = ""
    if any(u.startswith("chr") for u in unknown) != first_contig.startswith("chr"):
        hint = " (let op: 'chr'-prefix verschilt tussen BED en BAM)"
    logger.warning("Waarschuwing: %d contig(s) uit BED komen niet voor in de BAM: %s%s", len(unknown), examples, hint)


def merge_intervals(regions: Sequence[Region]) -> list[tuple[int, int]]:
    """Merge overlapping or touching regions (sorted by start) into disjoint intervals."""
    merged: list[list[int]] = []
    for start, end, _ in regions:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]
