"""Run the BAMalyze command and turn input and output failures into CLI errors."""

import argparse
from pathlib import Path

from pysam import SamtoolsError

from .bam import read_references
from .depth import calculate_depth


def _nonnegative_int(value: str) -> int:
    """Parse a nonnegative integer CLI argument."""
    try:
        depth = int(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError(f"invalid int value: {value!r}") from error
    if depth < 0:
        raise argparse.ArgumentTypeError("depth must be greater than or equal to 0")
    return depth


def main() -> None:
    """Run the depth visualization command.

    Read paths from the command line and write a new offline HTML report.

    Raises:
        SystemExit: For help, invalid arguments, or a processing failure.
    """
    parser = argparse.ArgumentParser(
        description="Export sequencing depth from an indexed BAM."
    )
    parser.add_argument("bam", type=Path, help="Coordinate-sorted BAM file")
    parser.add_argument("bai", type=Path, help="Matching BAI index")
    parser.add_argument(
        "--output", required=True, type=Path, help="Path for the new HTML file"
    )
    parser.add_argument(
        "--depth", type=_nonnegative_int, default=None, help="Red depth threshold line"
    )
    args = parser.parse_args()

    # Keep Bokeh out of package imports and CLI help.
    from .report import render_html, validate_output_path, write_html
    from .visualization import build_depth_layout

    try:
        validate_output_path(args.output)
        bam = args.bam.absolute()
        bai = args.bai.absolute()
        references = read_references(bam, bai)
        depth_bins = calculate_depth(bam, bai, references)
        layout = build_depth_layout(references, depth_bins, depth=args.depth)
        write_html(args.output, render_html(layout))
    except (OSError, ValueError, SamtoolsError) as error:
        parser.exit(1, f"{parser.prog}: error: {error}\n")
