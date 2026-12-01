"""Validate depth rows and summarize consecutive positions for each reference."""

from collections.abc import Iterable, Iterator
from itertools import batched
from pathlib import Path
from tempfile import TemporaryDirectory

from .bam import Reference, write_depth_rows
from .model import DepthBins

MAX_BINS = 5_000


def _position_depths(rows: Iterable[str], contig: str, length: int) -> Iterator[int]:
    """Yield one nonnegative depth per position, starting at position one.

    Raises:
        ValueError: If rows are malformed or do not cover the contig in order.
    """
    try:
        for position, row in zip(range(1, length + 1), rows, strict=True):
            name, coordinate, value = row.rstrip("\n").split("\t")
            depth = int(value)
            if name != contig or int(coordinate) != position or depth < 0:
                raise ValueError(f"expected a depth value at position {position}")
            yield depth
    except ValueError as error:
        raise ValueError(f"Unexpected depth output for {contig!r}: {error}") from error


def bin_width(length: int) -> int:
    """Return the smallest bin width that fits a positive length in MAX_BINS."""
    return (length + MAX_BINS - 1) // MAX_BINS


def bin_depth_rows(rows: Iterable[str], contig: str, length: int) -> DepthBins:
    """Summarize depth rows in bins, including the final bin if it is shorter.

    Args:
        rows: SAMtools depth rows for every position in the contig.
        contig: Expected reference name in every row.
        length: Positive length of the contig in bases.

    Returns:
        Position bounds and depth extrema in ascending order.

    Raises:
        ValueError: If the length is invalid or rows do not match the contig.
    """
    if length < 1:
        raise ValueError(f"Invalid reference length for {contig!r}: {length}")
    width = bin_width(length)
    data = DepthBins(start=[], end=[], minimum=[], maximum=[])
    for start, depths in zip(
        range(1, length + 1, width),
        batched(_position_depths(rows, contig, length), width),
        strict=True,
    ):
        data.start.append(start)
        data.end.append(start + len(depths) - 1)
        data.minimum.append(min(depths))
        data.maximum.append(max(depths))
    return data


def calculate_depth(
    bam: Path, bai: Path, references: Iterable[Reference]
) -> list[DepthBins]:
    """Calculate depth ranges for references in the supplied order.

    Args:
        bam: Coordinate-sorted BAM file.
        bai: Matching index to use explicitly.
        references: Reference names and lengths from the BAM header.

    Returns:
        One depth summary per reference, in the same order.

    Raises:
        ValueError: If a reference length or its depth rows are invalid.
        OSError: If the temporary depth file cannot be managed.
        pysam.SamtoolsError: If SAMtools cannot calculate depth.
    """
    datasets = []
    with TemporaryDirectory(prefix="bamalyze-") as directory:
        depth_path = Path(directory) / "depth.tsv"
        for contig, length in references:
            if length < 1:
                raise ValueError(f"Invalid reference length for {contig!r}: {length}")
            write_depth_rows(bam, bai, contig, depth_path)
            with depth_path.open(encoding="utf-8") as rows:
                datasets.append(bin_depth_rows(rows, contig, length))
    return datasets
