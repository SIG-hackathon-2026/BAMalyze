"""Read reference metadata and extract per-position depth from an indexed BAM."""

from pathlib import Path

import pysam

type Reference = tuple[str, int]


def read_references(bam: Path, bai: Path) -> list[Reference]:
    """Validate the BAM and BAI and read references in BAM header order.

    Returns:
        Pairs of reference names and their lengths in bases.

    Raises:
        ValueError: If either file is missing, the BAM or index is invalid,
            the BAM has no references, or the reference counts disagree.
        OSError: If the BAI header cannot be read.
    """
    for label, path in (("BAM", bam), ("BAI", bai)):
        if not path.is_file():
            raise ValueError(f"{label} is missing or is not a regular file: {path}")

    with bai.open("rb") as index:
        header = index.read(8)
    if len(header) != 8 or header[:4] != b"BAI\x01":
        raise ValueError(f"Invalid BAI header: {bai}")

    try:
        with pysam.AlignmentFile(
            str(bam), "rb", index_filename=str(bai), require_index=True, check_sq=False
        ) as alignment:
            if not alignment.is_bam:
                raise ValueError("the alignment file is not a BAM")
            references = list(zip(alignment.references, alignment.lengths, strict=True))
    except (OSError, ValueError) as error:
        raise ValueError(f"Cannot open BAM {bam} with BAI {bai}: {error}") from error

    if not references:
        raise ValueError(f"BAM has no reference sequences: {bam}")
    if int.from_bytes(header[4:], "little") != len(references):
        raise ValueError(
            f"BAM and BAI have different numbers of reference sequences: {bai}"
        )
    return references


def write_depth_rows(bam: Path, bai: Path, contig: str, output: Path) -> None:
    """Write SAMtools depth rows for one contig, including uncovered positions.

    Args:
        bam: Coordinate-sorted BAM file.
        bai: Matching index to use explicitly.
        contig: Exact reference name from the BAM header.
        output: Destination file, replaced if it already exists.

    Raises:
        pysam.SamtoolsError: If SAMtools cannot calculate depth.
    """
    # The region makes samtools use the explicit index. Braces quote contig names.
    pysam.samtools.depth(
        "-aa",
        "-r",
        f"{{{contig}}}",
        "-X",
        str(bam),
        str(bai),
        save_stdout=str(output),
    )
